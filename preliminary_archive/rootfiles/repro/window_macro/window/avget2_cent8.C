#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avget2_cent8()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:33 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-39.81428,-603128.5,225.6143,3417735);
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
   
   Double_t g_avg_et2_cent8_fx1129[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et2_cent8_fy1129[8] = { 715.1784, 7500.365, 107871.4, 544144.2, 1497904, 2924265, 4551225, 2678498 };
   Double_t g_avg_et2_cent8_fex1129[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et2_cent8_fey1129[8] = { 0.879793, 10.5234, 160.3479, 832.1266, 2328.89, 4611.267, 7244.711, 4308.713 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et2_cent8_fx1129,g_avg_et2_cent8_fy1129,g_avg_et2_cent8_fex1129,g_avg_et2_cent8_fey1129);
   gre->SetName("g_avg_et2_cent8");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et2_cent81129 = new TH1F("Graph_g_avg_et2_cent81129","Graph",100,0,185.8);
   Graph_g_avg_et2_cent81129->SetMinimum(1);
   Graph_g_avg_et2_cent81129->SetMaximum(3216692);
   Graph_g_avg_et2_cent81129->SetDirectory(nullptr);
   Graph_g_avg_et2_cent81129->SetStats(0);
   Graph_g_avg_et2_cent81129->SetLineWidth(2);
   Graph_g_avg_et2_cent81129->SetMarkerStyle(20);
   Graph_g_avg_et2_cent81129->SetMarkerSize(1.2);
   Graph_g_avg_et2_cent81129->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et2_cent81129->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent81129->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent81129->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent81129->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent81129->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent81129->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent81129->GetYaxis()->SetTitle("#bar{#LT E_{T}^{2} #GT} [GeV^{2}]");
   Graph_g_avg_et2_cent81129->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et2_cent81129->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent81129->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent81129->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent81129->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et2_cent81129->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et2_cent81129->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et2_cent81129->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et2_cent81129->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et2_cent81129->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et2_cent81129->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et2_cent81129);
   
   gre->Draw("apl");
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
      tex = new TLatex(0.19,0.75,"16-18%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
