#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent19()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-8.242653,227.8704,46.70836);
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
   
   Double_t g_avg_et_cent19_fx1060[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent19_fy1060[8] = { 0.2068406, 0.8167813, 2.432493, 6.04413, 11.22943, 17.9961, 26.39349, 33.81601 };
   Double_t g_avg_et_cent19_fex1060[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent19_fey1060[8] = { 0.0002411256, 0.0009608982, 0.002882602, 0.007233879, 0.01358315, 0.02197232, 0.03247081, 0.0419104 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent19_fx1060,g_avg_et_cent19_fy1060,g_avg_et_cent19_fex1060,g_avg_et_cent19_fey1060);
   gre->SetName("g_avg_et_cent19");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent191060 = new TH1F("Graph_g_avg_et_cent191060","Graph",100,0,185.8);
   Graph_g_avg_et_cent191060->SetMinimum(0);
   Graph_g_avg_et_cent191060->SetMaximum(43.96081);
   Graph_g_avg_et_cent191060->SetDirectory(nullptr);
   Graph_g_avg_et_cent191060->SetStats(0);
   Graph_g_avg_et_cent191060->SetLineWidth(2);
   Graph_g_avg_et_cent191060->SetMarkerStyle(20);
   Graph_g_avg_et_cent191060->SetMarkerSize(1.2);
   Graph_g_avg_et_cent191060->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent191060->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent191060->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent191060->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent191060->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent191060->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent191060->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent191060->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent191060->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent191060->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent191060->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent191060->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent191060->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent191060->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent191060->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent191060->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent191060->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent191060->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent191060->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent191060->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent191060);
   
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
      tex = new TLatex(0.19,0.75,"38-40%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
