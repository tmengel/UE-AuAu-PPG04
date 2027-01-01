#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent3()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:30 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-30.47681,227.8704,172.7019);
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
   
   Double_t g_avg_et_cent3_fx1044[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent3_fy1044[8] = { 0.7598076, 3.005592, 8.964856, 22.30522, 41.49606, 66.54517, 97.59052, 125.0331 };
   Double_t g_avg_et_cent3_fex1044[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent3_fey1044[8] = { 0.0004975588, 0.001982495, 0.005956571, 0.01495585, 0.0280888, 0.04548572, 0.06701928, 0.08642118 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent3_fx1044,g_avg_et_cent3_fy1044,g_avg_et_cent3_fex1044,g_avg_et_cent3_fey1044);
   gre->SetName("g_avg_et_cent3");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent31044 = new TH1F("Graph_g_avg_et_cent31044","Graph",100,0,185.8);
   Graph_g_avg_et_cent31044->SetMinimum(0);
   Graph_g_avg_et_cent31044->SetMaximum(162.543);
   Graph_g_avg_et_cent31044->SetDirectory(nullptr);
   Graph_g_avg_et_cent31044->SetStats(0);
   Graph_g_avg_et_cent31044->SetLineWidth(2);
   Graph_g_avg_et_cent31044->SetMarkerStyle(20);
   Graph_g_avg_et_cent31044->SetMarkerSize(1.2);
   Graph_g_avg_et_cent31044->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent31044->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent31044->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent31044->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent31044->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent31044->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent31044->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent31044->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent31044->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent31044->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent31044->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent31044->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent31044->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent31044->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent31044->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent31044->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent31044->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent31044->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent31044->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent31044->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent31044);
   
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
      tex = new TLatex(0.19,0.75,"6-8%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
