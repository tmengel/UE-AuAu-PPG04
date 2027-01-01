#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent5()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-26.05808,227.8704,147.6625);
   c->SetFillColor(0);
   c->SetBorderMode(0);
   c->SetBorderSize(2);
   c->SetTickx(1);
   c->SetTicky(1);
   c->SetLeftMargin(0.15);
   c->SetRightMargin(0.15);
   c->SetTopMargin(0.05);
   c->SetBottomMargin(0.15);
   c->SetFrameBorderMode(0);
   c->SetFrameBorderMode(0);
   
   Double_t g_avg_et_cent5_fx1046[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent5_fy1046[8] = { 0.6503546, 2.572074, 7.669088, 19.07879, 35.48475, 56.89812, 83.4404, 106.905 };
   Double_t g_avg_et_cent5_fex1046[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent5_fey1046[8] = { 0.000449927, 0.001792561, 0.005383015, 0.01350088, 0.02534579, 0.04103192, 0.06058609, 0.07822593 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent5_fx1046,g_avg_et_cent5_fy1046,g_avg_et_cent5_fex1046,g_avg_et_cent5_fey1046);
   gre->SetName("g_avg_et_cent5");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent51046 = new TH1F("Graph_g_avg_et_cent51046","Graph",100,0,185.8);
   Graph_g_avg_et_cent51046->SetMinimum(0);
   Graph_g_avg_et_cent51046->SetMaximum(138.9764);
   Graph_g_avg_et_cent51046->SetDirectory(nullptr);
   Graph_g_avg_et_cent51046->SetStats(0);
   Graph_g_avg_et_cent51046->SetLineWidth(2);
   Graph_g_avg_et_cent51046->SetMarkerStyle(20);
   Graph_g_avg_et_cent51046->SetMarkerSize(1.2);
   Graph_g_avg_et_cent51046->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent51046->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent51046->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent51046->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent51046->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent51046->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent51046->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent51046->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent51046->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent51046->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent51046->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent51046->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent51046->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent51046->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent51046->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent51046->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent51046->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent51046->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent51046->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent51046->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent51046);
   
   gre->Draw("ap");
   TLatex *   tex = new TLatex(0.19,0.85,"#it{#bf{sPHENIX}} Preliminary");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.8,"Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
      tex = new TLatex(0.19,0.75,"10-12%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
