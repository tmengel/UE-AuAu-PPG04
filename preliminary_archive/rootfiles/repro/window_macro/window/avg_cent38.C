#ifdef __CLING__
#pragma cling optimize(0)
#endif
void avg_cent38()
{
//=========Macro generated from canvas: c/c
//=========  (Fri Jan  1 04:21:31 2027) by ROOT version 6.32.06
   TCanvas *c = new TCanvas("c", "c",0,0,800,600);
   gStyle->SetOptStat(0);
   gStyle->SetOptTitle(0);
   c->Range(-40.21243,-0.7420614,227.8704,4.205015);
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
   
   Double_t g_avg_et_cent38_fx1079[8] = { 1, 4, 12, 30, 56, 90, 132, 169 };
   Double_t g_avg_et_cent38_fy1079[8] = { 0.01848071, 0.07287957, 0.2168529, 0.5386146, 1.00318, 1.609911, 2.365863, 3.044354 };
   Double_t g_avg_et_cent38_fex1079[8] = { 0, 0, 0, 0, 0, 0, 0, 0 };
   Double_t g_avg_et_cent38_fey1079[8] = { 6.440606e-05, 0.0002567201, 0.0007742241, 0.001949017, 0.003680825, 0.0059829, 0.008852232, 0.01142956 };
   TGraphErrors *gre = new TGraphErrors(8,g_avg_et_cent38_fx1079,g_avg_et_cent38_fy1079,g_avg_et_cent38_fex1079,g_avg_et_cent38_fey1079);
   gre->SetName("g_avg_et_cent38");
   gre->SetTitle("Graph");
   gre->SetLineWidth(2);
   gre->SetMarkerStyle(20);
   gre->SetMarkerSize(1.5);
   
   TH1F *Graph_g_avg_et_cent381079 = new TH1F("Graph_g_avg_et_cent381079","Graph",100,0,185.8);
   Graph_g_avg_et_cent381079->SetMinimum(0);
   Graph_g_avg_et_cent381079->SetMaximum(3.957661);
   Graph_g_avg_et_cent381079->SetDirectory(nullptr);
   Graph_g_avg_et_cent381079->SetStats(0);
   Graph_g_avg_et_cent381079->SetLineWidth(2);
   Graph_g_avg_et_cent381079->SetMarkerStyle(20);
   Graph_g_avg_et_cent381079->SetMarkerSize(1.2);
   Graph_g_avg_et_cent381079->GetXaxis()->SetTitle("A^{nxm} / A^{1x1}");
   Graph_g_avg_et_cent381079->GetXaxis()->SetRange(1,101);
   Graph_g_avg_et_cent381079->GetXaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent381079->GetXaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent381079->GetXaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent381079->GetXaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent381079->GetXaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent381079->GetXaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent381079->GetYaxis()->SetTitle("#bar{#LT E_{T} #GT} [GeV]");
   Graph_g_avg_et_cent381079->GetYaxis()->SetNdivisions(505);
   Graph_g_avg_et_cent381079->GetYaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent381079->GetYaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent381079->GetYaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent381079->GetYaxis()->SetTitleOffset(1.4);
   Graph_g_avg_et_cent381079->GetYaxis()->SetTitleFont(42);
   Graph_g_avg_et_cent381079->GetZaxis()->SetLabelFont(42);
   Graph_g_avg_et_cent381079->GetZaxis()->SetLabelSize(0.05);
   Graph_g_avg_et_cent381079->GetZaxis()->SetTitleSize(0.05);
   Graph_g_avg_et_cent381079->GetZaxis()->SetTitleOffset(1);
   Graph_g_avg_et_cent381079->GetZaxis()->SetTitleFont(42);
   gre->SetHistogram(Graph_g_avg_et_cent381079);
   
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
      tex = new TLatex(0.19,0.75,"76-78%");
   tex->SetNDC();
   tex->SetTextFont(42);
   tex->SetLineWidth(2);
   tex->Draw();
   c->Modified();
   c->SetSelected(c);
}
